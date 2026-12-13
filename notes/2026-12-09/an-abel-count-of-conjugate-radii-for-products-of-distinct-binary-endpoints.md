# An Abel count of conjugate radii for products of distinct binary endpoints

Let \(P\) be the monic irreducible polynomial of a nontorsion algebraic unit, with degree \(d\), logarithmic Mahler measure \(H\), and absolute discriminant \(\Delta\). At a prime \(p>2\sqrt\Delta\), let \(x\) be a root of \(P\bmod p\). Suppose an integer relation \(G=PC\) of degree \(w\) and coefficient one-norm \(B\) has \(C(x)\ne0\). Write \(M=B+1\), \(A_t\) for the image of digits in \([-M,M]\) on the first \(t\) powers of \(x\), and \(g_t\) for the logarithm of its **binary** support size. All constants below are absolute.

For a root \(\lambda\) put \(\eta_\lambda=|\ln|\lambda||\). For \(s\ge2w\) define
\[
 \mathcal A_P(s)=
   \sum_{k\ge1}\frac{e^{-k/s}}k\sum_{\lambda}e^{-2k\eta_\lambda}
   =-\sum_\lambda\ln(1-e^{-1/s-2\eta_\lambda}).
 \tag{1}
\]
Each series converges at finite \(s\). If \(N_P(v)\) counts roots in the closed annulus \(e^{-v}\le|\lambda|\le e^v\), then
\[
      \mathcal A_P(s)=\int_{1/s}^1 N_P(v)\,\frac{dv}{v}+O(d).
 \tag{2}
\]
Indeed both contributions of a root differ by an absolute constant from \(\ln\min(s,\max(1,1/\eta_\lambda))\), with value \(\ln s\) at zero. These are radii of the algebraic conjugates associated to the prime multiplier. Equation (1) describes precisely which spectral data this count uses.

Here is a finite estimate using **distinct endpoints**, with no assumption on their probabilities. For every \(k\ge1\), if
\[
 (s-w+1)H+\mathcal A_P(s)
       \ge d\ln(C_1 M^2 k t\,d w B)-\tfrac12\ln\Delta+\ln2,           \tag{3}
\]
then
\[
 |A_{2t+s-2}|\ \ge\
       \tfrac12\min\{p,\ |A_t|^2\exp(-C_2t/k)\}.                     \tag{4}
\]
In the underlying approximation, an integer scalar \(Q(x)\ne0\) has a real residual \(E\) of width \(s\), \(G\mid Q-E\), with \(\int_{\mathbb T}|E|\le (100M^2kt)^{-1}\). Existence of such a residual requires
\[
       (s-1)H+\mathcal A_P(s)\ge d\ln(100M^2kt)-O(d).                \tag{5}
\]
Thus the same weighted annulus count occurs in a sufficient and a necessary bound for this approximation. Its contribution in (3) can be used even when a few endpoints carry almost all of the probability of the fair input.

## Interpolation and the two bounds

Set \(m=1+\lfloor(s-w)/2\rfloor\), \(q=e^{-\eta}\). For \(s\ge2w\), \(\sum_{j<m}q^{2j}\) is within absolute constant factors of \((1-e^{-1/s}q^2)^{-1}\), uniformly including \(q=1\). Both are comparable to \(\min(s,1/(1-q^2))\) by the geometric series. Also \(\sum_{j<s}q^j\) is comparable to the same quantity. The [interpolation construction, (6)](the-marked-degree-cost-of-a-common-scalar-for-dense-binary-products.md#a-positive-fraction-of-fair-words-has-a-smaller-interpolation-cost) produces the required residual under (3). In its embedding radii replace \(48t\) by \(100M^2kt\). The product of the radii permits a nonzero point of the order of absolute norm at most \(2\sqrt\Delta<p\), and multiplying by \(C\) gives a scalar nonzero at \(x\).

Conversely every coefficient of a real residual \(E\) has magnitude at most \(\int_{\mathbb T}|E|\), with normalized Haar measure. Its value at \(\lambda\) therefore has magnitude at most \(\int |E|\cdot\max(1,|\lambda|)^{s-1}\sum_{j<s}q_\lambda^j\). These values are the conjugate values of \(Q\) at the marked factor. Their product in absolute value is a positive integer. Taking logarithms and comparing geometric series proves (5).

## Covering the distinct endpoints

Choose one digit tape per point of \(A_t\). For a real tape \(J\) its squared seminorm \(\int_{\mathbb T}|E||J|^2\) is a positive semidefinite quadratic form with trace \(t\int |E|\). The digit cube lies in the Euclidean ball of radius \(M\sqrt t\). In this seminorm its image therefore lies in an ellipsoid with squared semiaxes \(a_i^2\) summing to \(M^2t^2\int |E|\). Put \(R^2=M^2kt\int |E|\). The ellipsoid has a cover of radius \(R\) with \(\exp(O(t/k))\) centers.

For the covering bound, omit axes of length at most \(R/2\). The omitted component of each point has length at most \(R/2\) by the ellipsoid equation. In the remaining axes choose a maximal \(R/2\)-separated set. Disjoint balls of radius \(R/4\) about its points lie in the sum of the projected ellipsoid and the radius-\(R/4\) ball. This sum lies in the ellipsoid of semiaxes \(2(a_i+R/4)\), by the triangle inequality after rescaling each axis. Comparing volumes bounds the logarithm of the count by \(\sum_{a_i>R/2}\ln(Ca_i/R)\ll\sum_i a_i^2/R^2\). The separated set covers the projection, which proves the assertion also for a singular form. Here \(\int |E|>0\) by (5)'s norm argument.

Keep a fullest cell and subtract a fixed representative there from all its tapes. These difference tapes still have distinct endpoints and seminorm at most \(2R\). For any two differences \(J,L\), each coefficient of \(EJL\) has modulus at most \(4R^2\) by Cauchy–Schwarz in the defining integral. The six signed products needed when clearing a slope thus have residual coefficient magnitude at most \(24R^2\le 24/100\). Write \(Q-E=GV\) and round the coefficients of \(VF\) to nearest integers for each such sum of products \(F\). The integer tape \(QF-G\,\mathrm{round}(VF)\) has digits of magnitude at most \(24/100+B/2\le M\) on the first \(2t+s-2\) sites. Its value is \(Q(x)F(x)\). The [finite-field ratio-set bound (2)](how-a-short-dominant-relation-propagates-binary-growth-at-one-prime.md#squaring-all-the-dense-words) applied to the translated endpoints of the fullest cell now yields (4).

For fixed \(P,G\) with \(u\) unit-circle roots, \(\mathcal A_P(s)=u\ln s+O_P(1)\). At \(t\to\infty\), suppose \(\ln |A_t|\gg t\) along the chosen reductions. Taking \(k=(\ln\ln t)^2\) in (3)–(4) retains \(\ln|A_t|-o(t)\) in the chosen cell and permits
\[
 s=\frac dH\ln t-\frac uH\ln\ln t+O_{P,G}(\ln\ln\ln t).
\]
Here one can take the error positive and sufficiently large. For \(u>0\) the saving in auxiliary width relative to controlling every product grows unboundedly with \(t\). Inequality (5) gives the same first two terms for this required circle one-norm. This statement concerns distinct endpoints and allows arbitrary multiplicities of their binary representations.

## Propagation from a measured seed

Write \(\rho=\min(1,\ln |A_b|/b)\). For \(b\ge2w\) the following sufficient condition works for every \(n\ge b\) at the same prime:
\[
 bH\ge C_3 d\ln(2M^2dwB/\rho)
 \quad\Longrightarrow\quad
 g_n\gg\frac{1}{\ln(2B)}
             \min\{\ln p,\ (n/b)\ln |A_b|\}.                          \tag{6}
\]
To verify it put \(s_i=(i+1)b,\ t_0=b,\ t_{i+1}=2t_i+s_i\), so \(2^ib\le t_i\le3\cdot2^ib\). Use \(k_i=K(i+1)^2/\rho\) with \(K\) a sufficiently large absolute constant. At \(s_i\), the geometric series for each root is at least \(c b/(1+b\eta_\lambda)\), since \(m\ge b/4\). The product is at least \([c b/(1+2bH/d)]^d\) by AM–GM and \(\sum_\lambda\eta_\lambda=2H\). The remaining logarithmic cost per root in (3) is bounded by
\[
    \ln(C K M^2 d w B/\rho)
     +i\ln2+2\ln(i+1)+\ln(1+2bH/d).
\]
This is paid by \((s_i-w+1)H/d\ge(i+1)bH/(2d)\) under (6).

Until (4) yields \(|A_{t_{i+1}}|\ge p/2\), the quantities \(W_i=\ln(|A_{t_i}|/2)\) satisfy \(W_{i+1}\ge2W_i-C_2 t_i/k_i\). The total losses after division by \(2^{i+1}\) sum to \(O(b\rho/K)\). At the seed \(|A_b|\ge3\), so \(W_0\gg\ln |A_b|\) and \(K\) can be fixed to absorb the sum. After saturation monotonicity suffices. Finally the interval alphabet, translated to \([0,2M]\), can be encoded by \(\lceil\log_2(2M+1)\rceil\) binary words. This proves (6).

The annular criterion (3) records individual radii and the selected endpoint loss. The simpler sufficient seed test (6) discards those data. Neither supplies the initial prime-uniform lower bound for binary growth.

## How angular distribution limits the simultaneous gain

Let \(D_P\) be the supremum over arcs of the difference in absolute value between the fraction of root arguments in the arc and its normalized length. For any real residual \(E\) of width \(s\) taking the conjugate values of a nonzero algebraic integer as above, one also has
\[
  1\ \le\ e^{(s-1)H}
     \big[C\|E\|_{L^1}(\ln(2s)+sD_P)\big]^d.                          \tag{7}
\]
In particular, for \(H\le1,\ d\le s\le b,\ \|E\|_{L^1}\le1/b\),
\[
 (s-1)H\ \ge\ d\ln(b/s)+\tfrac d3\ln\!\big(d/\ln(2d)\big)-O(d).
 \tag{8}
\]
At bounded \(H\) and growing degree, (8) rules out initiating this common-scalar \(L^1\) argument at \(b=O(d/H)\) with auxiliary width \(s\le b\). The cost is already of order \(d\ln d\). At a polynomially bounded host (\(w,B\le d^C\) with fixed \(C\)), the sufficient condition for the fair-word version at \(s=b\) has this same order when \(w\le b/2\). This locates a loss in the interpolation method itself. It leaves open how rapidly the original binary support grows.

For (7), evaluation at each root, divided in absolute value by \(\max(1,|\lambda|)^{s-1}\), is bounded by the integral of \(|E(e^{it})|\) against
\[
 \left|\sum_{j=0}^{s-1}q_\lambda^j e^{ij(\arg\lambda-t)}\right|
      \le C\min\{s,\operatorname{dist}(\arg\lambda,t)^{-1}\}.
\]
Inside the disk this follows by coefficient reconstruction. Outside it use the reversed polynomial at \(1/\lambda\), and change \(t\) to \(-t\); its boundary modulus then gives exactly the original modulus. The bound follows by summing the geometric progression, since \(|1-qe^{i\phi}|\gg\operatorname{dist}(\phi,0)\) uniformly for \(0\le q\le1\), with circle distance in radians. At each \(t\), for \(1\le v\le s\), the fraction of angles at distance at most \(1/v\) is \(O(1/v+D_P)\). Layer integration bounds the mean kernel by \(O(\ln(2s)+sD_P)\). Use AM–GM on the normalized absolute evaluations and the nonzero integer norm to conclude (7).

Mignotte's angular discrepancy theorem gives \(D_P\ll(\ln(2d)/d)^{1/3}+(H/d)^{1/3}\). For \(s\ge d\), \(\ln(2s)/s\ll\ln(2d)/d\). Inserting these estimates in (7) under the displayed hypotheses gives (8). [Sector estimate as stated by Dixit and Kala, equation (1)](https://www.imsc.res.in/~anupdixit/Lehmer-p-adic-distribution.pdf)

A direct discriminant calculation improves the coefficient \(1/3\). For \(H\le1\), \(d\le s\le b\), either \(a=1\) or \(a=2\), and \(\int_{\mathbb T}|E|^a\le 1/b\), it gives
\[
 a(s-1)H\ \ge\ d\ln(b/s)+\tfrac d2\ln\!\big(d/\ln(2d)\big)-O(d).
 \tag{9}
\]
In particular the logarithmic degree loss persists for a quadratic-mean test at precision \(b^{-1/2}\).

Here are details of the angular bound needed for (9). Fold the roots to \(z_i=e^{-\eta_i}e^{i\theta_i}\), put \(\rho=1-1/d\), and write \(Z_j=d^{-1}\sum_i z_i^j\). Since
\[
 |1-z_i\overline z_l|
    \ge \frac{|\lambda_i-\lambda_l|}
              {\max(1,|\lambda_i|)\max(1,|\lambda_l|)},\qquad
 |1-\rho z|\ge\sqrt\rho\,|1-z|\quad(|z|\le1),
\]
the nonzero integral discriminant gives
\[
     \sum_{j\ge1}\frac{\rho^j}j|Z_j|^2
     =-\frac1{d^2}\sum_{i,l}\ln|1-\rho z_i\overline z_l|
     \le\frac{\ln d+2H+O(1)}d .
\]
For the first pointwise inequality the opposite-side case is equality, and the same-side case uses \(|z-w|\le|1-z\overline w|\) on the disk. For the energy identity the diagonal entries cost at most \(d\ln d\). The off-diagonal sum costs at most \(2(d-1)H-\ln\Delta-\tfrac12d(d-1)\ln\rho\).

The angular coefficient \(Y_j=d^{-1}\sum_i e^{ij\theta_i}\) differs from \(Z_j\) by at most \(2jH/d\). For \(1\le K\le\sqrt d\), Cauchy–Schwarz and the preceding energy yield
\[
  K^{-1}\sum_{j<K}|Y_j|
      \ll\sqrt{(\ln(2d)+H)/d}+KH/d .
\]
The Fejér kernel of order \(K\) has size \(\gg K\) at angles of distance at most \(1/K\) from zero, and all its Fourier coefficients have magnitude at most one. Applying it after rotation shows that the fraction of angles within \(1/K\) of any point is at most \(O(1/K)+O(K^{-1}\sum_{j<K}|Y_j|)\). For \(H\le1\), using \(K=\max(1,\lfloor\min(v,\sqrt d)\rfloor)\) proves the uniform upper bound \(O(1/v+\sqrt{\ln(2d)/d})\) for arcs of radius \(1/v\), for all \(v\ge1\). In the layer integral for (7) this gives \(O(\ln(2s)+s\sqrt{\ln(2d)/d})\), proving (9) at \(a=1\).

For \(a=2\), subharmonicity bounds each squared evaluation inside the disk by the Poisson integral of \(|E|^2\). This boundary function has Fourier support in \([-(s-1),s-1]\), so its Poisson integral is obtained exactly with the truncated kernel \(1+2\Re\sum_{j=1}^{s-1}q^j e^{ij\phi}\). Its absolute value satisfies the same \(O(\min(s,1/\operatorname{dist}(\phi,0)))\) bound. Outside the disk use reversal as in (7), now paying \(\max(1,|\lambda|)^{2(s-1)}\). Applying AM–GM to the squared evaluations proves (9).

## The geometric mean charges the full leading degree cost

For the same hypotheses as (9) one can in fact replace the half by one:
\[
    a(s-1)H\ \ge\
         d\ln(b/s)+d\ln\!\big(d/\ln(2d)\big)-O(d).                    \tag{10}
\]
Keep the preceding folded roots and put \(m=\max(1,\lfloor d/\ln(2d)\rfloor)\). Call a root good when \(\eta_i\le1/m\). The fraction discarded is \(\delta\le2mH/d=O(1/\ln(2d))\). It suffices to treat sufficiently large \(d\). Partition the circle into \(\lceil2\pi m\rceil\) equal intervals, and write \(w_j\) for the number of good roots in interval \(j\) divided by \(d\). Then
\[
                         \sum_j w_j^2\ll1/m .                          \tag{11}
\]
Indeed the harmonic polynomial on the closed disk
\[
 F_m(z)=m^{-1}\bigg(1+2\sum_{1\le l<m}(1-l/m)\Re z^l\bigg)
\]
is nonnegative by its Fejér boundary values and the minimum principle. It is bounded below by an absolute positive constant at \(z_i\overline z_j\) for good roots in the same interval, since \(|z_i\overline z_j|\ge e^{-2/m}\) and all angular cosines in the sum are at least \(\cos(1)\). Its average over **all** ordered pairs is \(m^{-1}(1+2\sum_{l<m}(1-l/m)|Z_l|^2)\ll m^{-1}+(\ln(2d)+H)/d\), by the discriminant energy above and \(\rho^l\gg1\). This proves (11).

Normalize \(|E|^a\) to integral one as a weight. For each interval let \(u_j\) be the supremum there of its convolution with the kernel \(C\min(s,1/\operatorname{dist})\) from the proof of (7) and (9). Then \(\sum_j u_j\ll s+m\ln(2m)\ll s\) for \(s\ge d\). In fact for any one integration angle only a bounded number of adjacent intervals cost \(O(s)\), and those at distance of order \(l/m\) cost \(O(m/l)\). On each good root in cell \(j\), the normalized evaluation \(|E(\lambda)|^a/(\|E\|_a^a\max(1,|\lambda|)^{a(s-1)})\) is at most \(u_j\). The remaining roots cost at most \(Cs\) each. For \(v_j=w_j/(1-\delta)\), the log-sum inequality and (11) give
\[
  \sum_j v_j\ln u_j
       \le \ln\sum_j u_j+\sum_j v_j\ln v_j
       \le \ln(Cs)+\ln\sum_j v_j^2
       \le \ln(Cs)-\ln m+O(1).
\]
Here \(\delta\) denotes the actual discarded fraction. Its cost \(\delta\ln m\) is bounded absolutely. Thus the geometric mean of all the normalized evaluations is at most \(Cs/m\). The nonzero integer norm and \(\|E\|_a^a\le1/b\) now give (10).

There is a direct version for the ordinary fair input. Suppose \(d\le s\le b,\ H\le1\) and the coefficients of \(EJL\) are bounded by one with probability at least \(0.999\) for two independent uniform sign tapes \(J,L\) of width \(b\). Then (10) applies with \(a=2\), up to \(O(d)\) in its right side. To see this put \(Z=\|EJL\|_{\mathrm{coeff},2}^2\). Orthogonality gives \(\mathbb E Z=b^2\|E\|_2^2\) with normalized circle measure. For any coefficient \(X=\sum c_{ij}J_iL_j\), condition on \(J\) and use the fourth-moment inequality for a sum of independent signs. Cauchy–Schwarz on the resulting squares of linear forms in \(J\) gives \(\mathbb E X^4\le9(\mathbb E X^2)^2\). Another Cauchy–Schwarz, summing over pairs of coefficients, yields \(\mathbb E Z^2\le9(\mathbb E Z)^2\). Paley–Zygmund gives probability at least \(1/36\) that \(Z\ge \mathbb E Z/2\). This intersects the prescribed bounded-coefficient event, where \(Z\le2b+s\le3b\). Consequently \(\|E\|_2^2\le6/b\). In (10) changing \(1/b\) to \(6/b\) costs only \(d\ln6\).

At the native algebraic unit, the first \(d\) powers have all \(2^d\) distinct binary sums by minimality of \(P\). They are also distinct at any reducing prime \(p>d^d e^{(d-1)H}\), by the integral norm bound for a nonzero binary difference. This supplies a universal starting width with exact growth. At \(b=s=d\), (10) shows that a common residual of either stated precision cannot use that starting width when \(d\) grows and \(H\le1\). More generally any successful test with \(d\le s\le b\) must have \(bH\gg d\ln d\) for large \(d\). Choosing the four multiplier words before the other two yields a sufficient two-norm test with half the leading auxiliary width of the one-norm scheme at a fixed source. [Adaptive product estimate and fixed-source precision, (1)–(3)](selecting-the-four-fixed-words-in-a-binary-product-at-one-prime.md)

For the original prime binary sum, the full distinct-endpoint estimate also gives a direct doubling inequality. Under the two-norm precision (5) in the selective multiplication paper, with error fraction \(0<\epsilon\le1/2\) and \(w\le s\le b\), let \(v_b=g_{2b}-g_b\). Then
\[
 v_b\ \ge\
 \frac{[\min(g_b,\ln p-g_b)-\epsilon b-\ln2]_+}{C\ln(2B)} .          \tag{12}
\]
Indeed the lower bound on \(\ln|A_{2b+s-2}|\) there is at least \(\min(\ln p,2g_b)-\epsilon b-\ln2\), since the interval alphabet includes the binary one. The binary-box bound gives \(\ln|A_{2b+s-2}|\le\ln|A_{3b}|\le g_b+C v_b\ln(2B)\). Combining the two gives (12), irrespective of the probabilities of the binary endpoints. [Two Euclidean covers and precision (5)](selecting-the-four-fixed-words-in-a-binary-product-at-one-prime.md#keeping-distinct-endpoints-by-two-euclidean-covers) · [Binary-box bound used after (4)](how-a-short-dominant-relation-propagates-binary-growth-at-one-prime.md#a-common-scalar-from-the-actual-word-removes-the-circle-condition)
